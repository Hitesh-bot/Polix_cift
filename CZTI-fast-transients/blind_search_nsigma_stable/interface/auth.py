import sqlite3
import os
from flask import Blueprint, render_template, request, redirect, url_for, flash, session, current_app
from werkzeug.security import generate_password_hash, check_password_hash
from itsdangerous import URLSafeTimedSerializer, SignatureExpired, BadSignature
from flask_mail import Message
from .database import AuthDatabaseManager
from .config import auth_db_path  # Use the path from config.py

auth_db_manager = AuthDatabaseManager(auth_db_path)
auth = Blueprint('auth', __name__)

def send_email(subject, recipients, html_body):
    """Send an email using Flask-Mail."""
    from .app import mail  # Import here to avoid circular import
    msg = Message(subject=subject, recipients=recipients, html=html_body)
    try:
        mail.send(msg)
    except Exception as e:
        current_app.logger.error(f"Failed to send email: {str(e)}")
        flash("An error occurred while sending the email. Please try again later.", "danger")


# Email Verification Functions
def generate_verification_token(email):
    """Generate a timed token for email verification"""
    with current_app.app_context():
        serializer = URLSafeTimedSerializer(current_app.config['SECRET_KEY'])
    return serializer.dumps(email, salt='email-verification')

def send_verification_email(email):
    """Send email verification link to new user"""
    token = generate_verification_token(email)
    verify_url = url_for('auth.verify_email', token=token, _external=True)
    html_body = f"""<p>Please verify your email by clicking:
           <a href=\"{verify_url}\">Verify Email</a></p>
           <p>This link expires in 24 hours.</p>"""
    send_email("Verify Your Email - CIFT Registration", [email], html_body)


def send_approval_confirmation(email):
    """Send confirmation when user is approved by admin"""
    login_url = url_for('auth.login', _external=True)
    html_body = f"""<p>Your account has been approved!</p>
           <p><a href=\"{login_url}\">Click here to login</a></p>"""
    send_email("Your CIFT Account Has Been Approved", [email], html_body)

# Database Helper Functions
def get_superusers():
    """Fetch all superusers for registration dropdown"""
    conn = sqlite3.connect(auth_db_path)
    cur = conn.cursor()
    cur.execute("SELECT id, first_name, last_name, email FROM users WHERE role='superuser'")
    superusers = cur.fetchall()
    conn.close()
    return superusers


def add_unverified_user(user_data):
    """Add new user to unverified_users table"""
    conn = sqlite3.connect(auth_db_path)
    try:
        cur = conn.cursor()
        cur.execute('''INSERT INTO unverified_users 
                     (first_name, last_name, institute, designation, phone,
                      email, password, role, superuser_id)
                     VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)''',
                  tuple(user_data.values()))
        conn.commit()
        return True
    except sqlite3.IntegrityError:
        return False
    finally:
        conn.close()

# Routes
@auth.route('/register', methods=['GET', 'POST'])
def register():
    # Fetch superusers for the dropdown
    superusers = auth_db_manager.get_superusers()  # Ensure this method is implemented
    
    if request.method == 'POST':
        # auth_db_manager.setup_database()        
        first_name = request.form['first_name']
        last_name = request.form['last_name']
        designation = request.form['designation']
        institute = request.form['institute']
        phone = request.form['phone']
        email = request.form['email']
        role = request.form['role']
        password = request.form['password']
        confirm_password = request.form['confirm_password']
        superuser_id = request.form.get('superuser_id')
       
        if password != confirm_password:
            flash("Passwords do not match!", "danger")
            return redirect(url_for('auth.register'))

        hashed_password = generate_password_hash(password, method='pbkdf2:sha256')
        # success = auth_db_manager.add_user(email, hashed_password, role)
        #check if databse already exlogging.basicConfig(
#     filename='app.log',  # Log file name
#     level=logging.INFO,  # Or DEBUG, ERROR etc.
#     format='%(asctime)s - %(levelname)s - %(message)s')ists if yes then create user
        success = False
        # if not then create database and user
    #     if not auth_db_manager.check_database_exists():
    #         auth_db_manager.setup_database()
    #         flash("Database created successfully!", "success")
    #     else:
    #         success = auth_db_manager.add_user(first_name, last_name, institute, designation, phone, email, hashed_password, role)
    #     if success:
    #         flash("Registration successful! Please log in.", "success")
    #         return redirect(url_for('auth.login'))
    #     else:
    #         flash("Email already exists!", "danger")

    # return render_template('register.html')

        if not auth_db_manager.check_database_exists():
                auth_db_manager.setup_database()
                flash("Database created successfully!", "success")
                return redirect(url_for('auth.register'))

        # Check if email exists in either users or unverified_users
        if auth_db_manager.email_exists(email):
            flash("Email already exists!", "danger")
            return redirect(url_for('auth.register'))

        # Add to unverified_users table
        success = auth_db_manager.add_unverified_user(
            first_name=first_name,
            last_name=last_name,
            institute=institute,
            designation=designation,
            phone=phone,
            email=email,
            password=hashed_password,
            role=role,
            superuser_id=superuser_id
        )

        if success:
            # Send verification email
            send_verification_email(email)
            flash("Registration successful! Please check your email for verification.", "success")
            return redirect(url_for('auth.login'))
        else:
            flash("Registration failed. Please try again.", "danger")

        return render_template('register.html')

    return render_template('register.html', superusers=superusers)


@auth.route('/verify-email/<token>')
def verify_email(token):
    try:
        serializer = URLSafeTimedSerializer(current_app.config['SECRET_KEY'])
        email = serializer.loads(token, salt='email-verification', max_age=86400)
    except:
        flash("Invalid or expired verification link", "danger")
        return redirect(url_for('auth.register'))

    conn = sqlite3.connect(auth_db_path)
    cur = conn.cursor()
    # Mark as verified
    cur.execute('''UPDATE unverified_users 
                  SET verification_status='verified' 
                  WHERE email=?''', (email,))
    # Get user data for approval request
    cur.execute('''SELECT * FROM unverified_users WHERE email=?''', (email,))
    user = dict(zip([col[0] for col in cur.description], cur.fetchone()))
    conn.commit()
    conn.close()
    # Import admin function to send approval request
    from .admin import send_superuser_approval_request
    send_superuser_approval_request(user)
    flash("Email verified! Your account is pending superuser approval.", "success")
    return redirect(url_for('auth.login'))




@auth.route('/login', methods=['GET', 'POST'])
def login():
    if request.method == 'POST':
        email = request.form['email']
        password = request.form['password']
        print(f"Attempting login for email: {email}")  # Debugging output
        print(f"Password: {password}")  # Debugging output
        user = auth_db_manager.get_user_by_email(email)
        print(f"User fetched: {user}")  # Debugging output
        with auth_db_manager.connect() as conn:
            cur = conn.cursor()
            users = cur.execute("SELECT email FROM users").fetchall()
            print("Emails in DB:", users)
        if user and check_password_hash(user[2], password):
            print(f"User authenticated: {user[2]}")  # Debugging output
            session['first_name'] = user[3]
            session['email'] = user[1]
            session['role'] = user[8]
            print("first_name", session['first_name'])  # Debugging output
            print("email", session['email'])  # Debugging output
            print("role", session['role'])
            #  Log to changelog table
            auth_db_manager.log_change(
                user_email=email,
                action="User logged in successfully"
            )

            # Update the log call to include email
            auth_db_manager.log_db_access(
                action="User login",
                user_email=email,
                table_accessed="users",
                query_type="SELECT"
            )

            #  Optional: Log to file too
            # logging.info(f"Login successful for {email}")

            flash("Login successful!", "success")
            return redirect(url_for('home'))
        else:
            # Log the failed attempt (no personal info revealed)
            auth_db_manager.log_change(
                user_email=email,
                action="Failed login attempt"
            )

            # logging.warning(f"Failed login attempt for {email}")
            flash("Invalid credentials, please try again.", "danger")

    return render_template('login.html')


@auth.route('/logout')
def logout():
    session.clear()
    flash("Logged out successfully.", "success")
    return redirect(url_for('auth.login'))


@auth.route('/forgot-password', methods=['GET', 'POST'])
def forgot_password():
    if request.method == 'POST':
        email = request.form['email']
        user = auth_db_manager.get_user_by_email(email)
        if not user:
            flash('No user found with that email.', 'danger')
            return render_template('forgot_password.html')
        # Generate token
        serializer = URLSafeTimedSerializer(current_app.config['SECRET_KEY'])
        token = serializer.dumps(email, salt='password-reset')
        reset_url = url_for('auth.reset_password', token=token, _external=True)
        html_body = f"""
            <p>To reset your password, click the link below:</p>
            <p><a href='{reset_url}'>Reset Password</a></p>
            <p>This link will expire in 1 hour.</p>
        """
        send_email("CIFT Password Reset", [email], html_body)
        flash('A password reset link has been sent to your email.', 'info')
        return redirect(url_for('auth.login'))
    return render_template('forgot_password.html')

@auth.route('/reset-password/<token>', methods=['GET', 'POST'])
def reset_password(token):
    serializer = URLSafeTimedSerializer(current_app.config['SECRET_KEY'])
    try:
        email = serializer.loads(token, salt='password-reset', max_age=3600)
    except (SignatureExpired, BadSignature):
        flash('The password reset link is invalid or has expired.', 'danger')
        return redirect(url_for('auth.forgot_password'))
    if request.method == 'POST':
        password = request.form['password']
        confirm_password = request.form['confirm_password']
        if password != confirm_password:
            flash('Passwords do not match.', 'danger')
            return render_template('reset_password.html')
        hashed_password = generate_password_hash(password, method='pbkdf2:sha256')
        conn = sqlite3.connect(auth_db_path)
        cur = conn.cursor()
        cur.execute('UPDATE users SET password=? WHERE email=?', (hashed_password, email))
        conn.commit()
        conn.close()
        # Log the password reset
        auth_db_manager.log_change(user_email=email, action='Password reset via forgot password')
        flash('Your password has been reset. Please log in.', 'success')
        return redirect(url_for('auth.login'))
    return render_template('reset_password.html')



